# vlife — Variational Life Lab

A small, tested research code base. It asks one question:

> Does an information-theoretic score of organisation (Φ) predict whether a structure survives, in simple stochastic worlds?

The work started with a roadmap of seven steps (S0–S6). It then went on to a sharper question, with proofs: when can
a cell throw away part of a signal and lose nothing? See "After S0 to S6" below. Each step has rules that were written
**before** its data existed, then a run, then results. Post-hoc checks are labelled as such. The full history is in
`docs/`.

## Results in short

All results below use the corrected code (see "Code review" below).

| Step | Question | Main result | Details |
|---|---|---|---|
| S0 | Do the shipped results reproduce? Are the references right? | Yes (largest change 0.003). All 62 references match Crossref. | `docs/RESULTS.md`, `docs/REFERENCES.md` |
| S1 | Does the result hold when τ, p_out, N and the noise change? | No for the original Φ: it predicts life in 3 of 9 settings only (τ 0.5 and the two D-test settings). Persistence C predicts life in all 9 settings. | `docs/S1.md`, `docs/RERUN.md` |
| S1b | A complexity term that does not depend on units | P + C − 0.25·TC predicts life in all 9 settings. | `docs/S1b_unitfree.md` |
| S2 | Does C rate passive "rocks" like drive-sustained oscillators? | Cutting the drive separates the two classes. At a long lag, C rates rocks slightly higher than oscillators (AUC 0.57 [0.51, 0.65] over 7 draws of units). One draw of units shows this only 2 times in 7. | `docs/S2.md` |
| S2c | A dissipation term in Φ | Tracks life where the drive builds the structure. Hurts where the drive only stirs it. | `docs/S2c.md` |
| S3 | Does information pay when it is used? | Yes: breaking the sensor–actuator link shortens life about 3.5 times. | `docs/S3.md` |
| S4 | Population growth rate as viability | Ranks like the mean exit time, because lives are near exponential. | `docs/S4.md` |
| S5 | Boundaries by conditional independence | Planted blankets are found. The static blanket breaks down as the drive grows. The dynamic one stays exact. | `docs/S5.md` |
| S6 | Replication, heredity, selection, mutation (Gray–Scott spots) | Selection and transmission terms are measured per generation, with a neutral control. No sharp error threshold, also with twice the generations (S6d). The faster type survives better than a mean-field model predicts. The reason is not known: the type does not stay at the colony edge (S6e). | `docs/S6.md` |

Overall status of S0 to S6, and what would count as support for the theory: end of `docs/ROADMAP.md`.

## After S0 to S6: the niches and the papers (state of 2026-12-23)

S0 to S6 asked whether a score predicts survival. The work after them asks a sharper question, with proofs: **when can
a cell throw away part of a signal and lose nothing?** Theorem 4 gives a yes-or-no test for a linear pathway. Each
letter below is a "niche", a self-contained piece of work with its own rules file in `docs/`.

| Niche | Question | Main result | Docs |
|---|---|---|---|
| A, B, C | Dissipation parts and life. Exact semantic information in linear systems | Only the oscillation across a boundary costs life (A5). Exact information terms (B, C) | `docs/A.md`, `B.md`, `C.md` |
| D | Negative controls for semantic information | Zero-information controls stay the same in 14 variants. The threshold of the forager stays unexplained | `docs/D.md`, `D2open.md`, `D8.md` |
| E | Every bit counts, past the linear case | With a Gaussian signal every bit counts, also for a non-linear receptor. CheY-P passes 95 % of the bits of the kinase, a motor 42 % | `docs/E.md`, `E6.md`, `E7.md`, `E8.md` |
| F | A map of the free choices of Causal Leverage Density (CLD) | The verdict of CLD on passive units depends on the time of the measure. With the same grid the copy is exact, and the explanation of paper F passes all three tests (F1bias) | `docs/F.md`, `F1bias.md` |
| G | Does the transfer entropy bound of papers B and C hold after the first step? | No. It fails in 16 % of the systems of one family at τ = 64. `paper_bc/` has the correction | `docs/G.md` |
| H | Does the heat of the agent bound its semantic information? | It holds in 2400 random systems, but a search finds a counterexample, where the gain in viability is almost zero | `docs/H.md` |
| I | One package with the negative controls | `semcontrols/`. No reference score passes all four tests | `docs/I.md` |
| J | How much information does a system use, and what does it pay? | The used flow U, a measure of used information with a heat price, tested in a million chemical networks | `docs/J.md`, `J7.md`, `J8.md`, `J13.md` |
| K | The sieve of BioModels | **About one signal pathway in four (25.9 %, in 53 of 87 models) can carry useless bits.** The cause is almost always two paths of opposite sign. In 99 % of the helpful linear systems of J no causal filter removes bits without a loss (K5) | `docs/K.md`, `K1*.md`, `K2.md` to `K8.md` |
| PE, PEz, PEm | Does the label of K survive the parameter uncertainty of measured data? | **Yes, in part.** 2816 pathways stay "calm B" in at least 95 % of the parameters that the data permit, in 3 PEtab models (PE). Half of the "calm B" labels depend on the parameters. PEz and PEm give "no": too few models have enough samples | `docs/PE.md`, `PEz.md`, `PEm.md` |
| SR, SG | Simpler rules: the step response, and the wiring diagram | The step rule is classical control theory. The wiring diagram alone decides only 1 to 6 % of the pathways | `docs/SR.md`, `SG.md` |
| S1 to S4 (phase 7) | Does a measured cell waste bits? Retina, yeast, *E. coli*, brain | **No discovery.** S3 confirms paper E. S1, S1N and S4 give no new fact. S2 has one candidate (Sfp1 with H₂O₂), but its control fails | `docs/S1R.md`, `S1N.md`, `S2Y.md`, `S3E.md`, `S4C.md` |

### The papers

Five papers are compiled drafts. None is on arXiv.

| Paper | Source | State |
|---|---|---|
| D | `paper_d/` | Draft 4, with the sweep over the open choices (D2) and the check of 2026-12-23 |
| E | `paper_e/` | Draft 3, with section 5 (E6, E6b, E7, E8) and the check of 2026-12-23 |
| F | `paper_f/` | Draft 3, with the test F1bias-g and the check of 2026-12-23 |
| J | `paper_j/` | Ready, with T4, the price in ATP, J8 and J13 |
| K | `paper_k/` | Draft 5, with all the K results, SR, SG and the parameter checks (PE, PEz, PEm) |

`paper/` and `paper_bc/` are the two older papers of niches A, B and C.

### What comes next

- `docs/ROADMAP_NEXT.md` is the live roadmap (phases 0 to 12). Phases 2 to 7 are finished. Phase 9 is dropped.
- `docs/IDEE_2026-12-22.md`, `docs/IDEE_2026-12-24.md`, `docs/IDEE_2026-12-26.md`, `docs/IDEE_2026-12-27.md` and
  `docs/IDEE_2026-12-30.md` hold the ideas of six searches with agents. The last three start from our own base, and phases
  10 to 12 use them.
- `docs/ROADMAP.md`, `ROADMAP_ABC.md`, `ROADMAP_DI.md`, `ROADMAP_J.md` and `ROADMAP_K.md` are the earlier roadmaps,
  kept as history.

### Code review

A review of the numerical code (`docs/code_review.md`, 2026-11-04) found 13 problems. Two were serious:

1. The exit check biased life times upward, and more for fast structures. A Brownian-bridge correction now removes the bias.
2. E4 used only 46 % of the merge pairs. It now uses all of them.

Every problem has a fix or a note, and the affected steps were run again. All conclusions in the table above hold on the
corrected data. The effect sizes changed. `docs/RERUN.md` gives the old and the new numbers. `docs/night_log.md` is the
log of the reruns.

## Layout

| Path | What |
|---|---|
| `src/vlife/` | The library: Gaussian information terms, worlds, viability, estimators, and the models of each step |
| `src/vlife/gaussian.py`, `worlds.py`, `functional.py`, `viability.py` | Linear (OU) worlds, exact information terms, exit-time viability, growth rate |
| `src/vlife/agency.py` | S3: a linear homeostat (sensor, memory, actuator) |
| `src/vlife/nonlinear.py` | S2: inertial units (rocks, active oscillators) |
| `src/vlife/blankets.py` | S5: planted structures and Markov-blanket detectors |
| `src/vlife/grayscott.py`, `grayscott2.py`, `gs_opencl.py`, `gpu_noise.py` | S6: Gray–Scott spots (numpy, numba, GPU with OpenCL), the spot tracker and the GPU noise |
| `experiments/` | One script per experiment (`e0` … `e14`, plus `s1_*`, `s1b_*`, `s2b_*`, `c1_*` and `c5_*`). Each script writes to `results/` |
| `results/` | Reports (`*_report.md`, `*.json`), figures, logs and simulation data (`*.pkl`). The suffix `_v2` marks results made with the corrected exit check |
| `results_shipped/` | The results that came with the original zip, kept to compare against |
| `DATA.md`, `data_checksums.sha256` | The list of all data sets, with the large files that are not in git and their checksums |
| `docs/` | Theory, rules and results of each step, provenance of every formula, references, the code review and the reruns |
| `tests/` | 124 tests (`pytest`), 11 of them for the niche K code. The OpenCL tests also run on a CPU with `pip install "pyopencl[pocl]"` |
| `legacy/` | The original script that started the project |

## How to run

You need Python 3.10 or later. On Windows, use PowerShell or Git Bash.

1. Create an environment and install the packages:

   ```bash
   python -m venv .venv
   .venv/Scripts/python -m pip install -r requirements.txt
   ```

   On Linux or macOS, use `.venv/bin/python` instead of `.venv/Scripts/python`.

   For the exact versions of our runs, install `requirements-lock.txt` in place of `requirements.txt`. Niche K
   also needs libroadrunner: `cluster/requirements-lock.txt` has the versions of that run.

2. Run the tests (about 2 minutes):

   ```bash
   .venv/Scripts/python -m pytest -q tests
   ```

   The GPU tests are skipped if no OpenCL device is found.

3. Run an experiment from the `experiments` folder:

   ```bash
   cd experiments
   ../.venv/Scripts/python e5_agency.py --tag _v2
   ```

### Experiments and run times

`e3_phi_vs_viability.py` and `e5_agency.py` use the corrected exit check (`--bridge`) and common random numbers (`--crn`)
by default. To run the old method, add `--no-bridge --no-crn`.

Times are for the PC used here: Intel i5-6500 (4 cores) and AMD RX 580.

| Step | Command (from `experiments/`) | Time |
|---|---|---|
| S0 | `python run_all.py` (E0–E4 with the old method, to compare with `results_shipped/`). Add `--corrected` for the corrected method | about 30 min |
| S1 | `python e3_phi_vs_viability.py --p_out 0.2 --tag _p0.2_v2` (one setting; `docs/RERUN.md`, C5, lists all 9), then `python e4_merging.py --tag _p0.2_v2`. After all settings: `python s1_summary.py --suffix _v2` | S1_TIME per setting |
| S1b | `python s1b_unitfree.py --suffix _v2` (needs the S1 data) | a few minutes |
| S2 | `python e6_fluxcut.py`, then `python e6b_rockmemory.py`. More draws of units: `docs/S2.md` | 11 min, 15 min |
| S2c | `python e7_dissipation.py --s1_suffix _v2` (needs the S1 baseline, the S1 D-test r 3, S2 and S2b data) | 1 min |
| S3 | `python e5_agency.py --tag _v2`, then `python e5b_lag.py --tag _v2` | 3 min, 1 min |
| S4 | `python e9_growth.py --tag _v2 --wide_tag _p0.2_v2` (needs the S1 data) | 1 min |
| S5 | `python e8_blankets.py --calibrate`, then `python e8_blankets.py` | 2 min |
| S6 | `python e10_grayscott.py --pilot`, then `python e10_grayscott.py` | 10 min |
| S6b | `python e11_selection.py --pilot`, then `python e11_selection.py --workers 5` (GPU) | 5 min, 11 min |
| S6c | `python e12_mutation.py --workers 5` (GPU) | 25 min |
| S6d | `python e13_long.py --m0`, `python e13_long.py --b1`, then `python e13_long.py` (numba, 600 × 600) | several hours on 4 cores |
| S6e | `python e14_edge.py` (numba) | about 15 min |

Most scripts use all CPU cores through `--workers` (default 4). Set `OMP_NUM_THREADS=1` when you run several processes
at the same time.

### GPU (S6b, S6c)

`src/vlife/gs_opencl.py` runs the Gray–Scott grid on an OpenCL GPU in double precision (about 65 times faster than the
numba version on the RX 580). It needs `pyopencl` and a GPU driver with OpenCL and float64 support. Tests check the GPU
kernel against the numba kernel, the numba kernel against the numpy code, and the GPU noise against a numpy reference.

## Notes

- **Seeds.** Every run uses a fixed seed (mostly 2026), so the numbers in `docs/` can be reproduced.
- **Data files.** The simulation data (`*.pkl`, several hundred MB) are not in this repository. The reports, JSON
  summaries, figures and logs in `results/` are. To get the data, run the experiments above. Some analyses (S1b, S2c, S4)
  read data from earlier steps, so run the steps in order. Load only pickle files that you made yourself or trust.
- **References.** Every formula in the code has a `[Key]` tag. `docs/REFERENCES.md` resolves it (with DOIs), and
  `docs/PROVENANCE.md` says whether it is established, adapted, a hypothesis or new.
- **The original README** of the zip is in `docs/README_v0.md`.

## Licence

The code is under the MIT licence (`LICENSE`). The texts, figures and data are under CC BY 4.0
(`LICENSE-CC-BY-4.0.md`, which also says which licence applies to which file). Data of other people keep their own
licence.
