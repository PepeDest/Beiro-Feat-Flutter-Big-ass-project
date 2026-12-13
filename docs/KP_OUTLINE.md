# KP. Outline of the short paper on niche K (draft 1, 2026-12-13)

This file is the plan of the paper. The LaTeX goes in `paper_k/` after the user agrees with the plan. Every number
below comes from a `docs/K*.md` file and its results file. Nothing here is new data.

## Working title

"Every bit counts, or not: a test for wasted information, applied to 1075 models and seven data sets"

Other choices: "A law or an exception? Wasted bits in biochemical models and in living cells".

## The message in three sentences

1. Theorem 4 gives a condition that is both necessary and sufficient: a causal garbling can remove information
   without a loss of viability if and only if a function Φ(t), made of the kernel and the signal, takes a negative
   value (or Ψ < 0).
2. In the curated models of BioModels, one signal pathway in four (25.9 %, in 53 of 87 models) can carry wasted bits.
   Almost all of these come from two paths of opposite sign (an incoherent feed-forward in the wide sense).
3. In seven sets of single-cell or single-animal data, every test that we could do gives "calm A" or "calm": no
   measured response or signal shows wasted bits. But most of these tests are weak, and we say why.

## Sections and their sources

| # | Section | Content | Source |
|---|---|---|---|
| 1 | Introduction | Semantic information (Kolchinsky and Wolpert). Paper E gives a sufficient condition (calm signal, K̂ > 0). The question: is "every bit counts" a law or an exception? | paper E, `docs/ROADMAP_K.md` |
| 2 | Theorem 4 | The setting, Φ(t) and Ψ, the claim (a), (a′), (b), the all-pass witness. Corollary 4.1 (calm signal: a real zero of K̂ in the right half plane). Corollary 4.2 (one oscillating mode: the timing margin \|φ\| < π/2 − θ). Corollary 4.3 (residues for linear systems) | `docs/K.md`, `docs/proofs_k/PROOFS.md` and its check script (11 checks) |
| 3 | The sieve of BioModels (K1, K1n, K1-r) | 1075 curated models, families I (signals) and II (flux inputs). The noise floor (K1n): 25.9 % "calm B" in family I, 13.9 % in family II. The exact Jacobian (K1-r) changes 11 of 4778 labels (1290 → 1293) | `docs/K.md`, `docs/K1r.md` |
| 4 | What makes a pathway "calm B" (K1-m) | 99.8 % of the resolved "calm B" pathways have two paths of opposite sign. A lemma: negative feedback alone never gives "calm B", and the data have no exception. But only 28 % of the incoherent pathways are "calm B". 82 % of the "calm B" pathways are in 14 models of metabolism | `docs/K1m.md` |
| 5 | Linear systems of niche J (K5) | 1388 helpful systems of J1: 1367 in case (a), 21 in case (b). The chemical networks of J3: 397 607 (a), 30 876 (b) | `docs/K.md` (K5) |
| 6 | Swimmers (K3, K3p), models only | *V. alginolyticus* with the *E. coli* kernel uses every bit, with a margin of about 10 %. A pathway 1.84 times slower wastes bits. *P. putida*: one reversal alone wastes no bits | `docs/K3.md`, K3p in `docs/ROADMAP_NEXT.md` |
| 7 | Data (K2, K4a, K4b, K4c, K4d, K7, K8) | One table: data set, licence, what we test, the label counts, why the test is weak. See below | each `docs/K*.md` |
| 8 | The rules that failed | One table of every pre-registered rule that failed, with the reason found after the run. See below | each `docs/K*.md` |
| 9 | Discussion | Models allow wasted bits often (one in four). The measured responses do not show them. Possible reasons: the tests see short windows, cell noise hides small sign changes, and models of metabolism are not signal pathways. What experiment would decide: a long kinase step response, or a direct measure of a real zero of K̂ | none |
| A | Appendix | The full proof, the numerical methods, the smoke tests | `docs/proofs_k/`, the docs |

## Table for section 7 (the data)

| Step | Data (licence) | What is tested | Result | Why the test is weak |
|---|---|---|---|---|
| K2 | *E. coli* kinase FRET, Dryad nvx0k6dzz (CC0) | Sign of R̂(λ) of step responses | 710 of 710 resolved groups "calm A". 0.52 % of the resolved cells "calm B" | 4 s window, no slow adaptation |
| K4a | ERK with random light pulses, Zenodo 7808385 (CC BY 4.0) | Real zeros of the fitted kernel | "calm A" in 5 of 6 files | The linear fit fails on held-out data |
| K4b | Msn2 in yeast, Dryad 97vt8 and Zenodo 2755026 | Real zeros of the fitted kernel | No conclusion (artefacts in the kernels) | The linear fit fails |
| K4c | NF-κB after TNF, Dryad th18q (CC0) | Sign of R̂(λ) | Mean "calm A" in all phases of the cycle. 1 of 99 cells "calm B" | The smoke test fails by one cell |
| K4d | NF-κB in macrophages, 5 ligands, Dryad 8cz8w9h3d (CC0) | Sign of R̂(λ) | 14 of 19 groups "calm A", 1 "calm B" (a weak, slow response) | No frames before the stimulus |
| K7 | Walking flies in smoke, Dryad 4j0zpc87z (CC0) | Is the signal CM? | Upwind, crosswind and odor signals "calm-compatible" | Tests the signal only, no kernel |
| K8 | *E. coli* with ampicillin, Dryad rr4xgxdbj (CC0) | Sign of R̂(λ) of growth | 377 resolved cells "calm A", 8 "calm B". 79 % unresolved | Very noisy, the smoke test fails by 0.07 points |

## Table for section 8 (the rules that failed)

| Rule | What failed | The reason found after the run (post hoc) |
|---|---|---|
| K1b | Jacobian check: 81 % of the models, limit 95 % | roadrunner stops in 29 models. K1-r: near-zero species and a step of 10⁻¹⁵ |
| K1c | Integral check: 86 % of the points | Double precision limit (K1-r repeats it with a log-scale integral) |
| K1d | 5 witness points with label B | A coarse ε grid |
| K5a | Residue formula: error 6.45 × 10⁻⁴ | The frequency grid of J |
| K5f | 104 networks of case (a) without p = 1 | The absolute tolerance of `used_flow` |
| K1m-a, K1m-4 | Reduced labels and a 95 % limit (93.6 %) | Numerical, see `docs/K1m.md` |
| K1r-b | 91.4 % of the models, limit 95 % | Species with x almost 0 |
| K1r-c | 16 points | 3 in a model with near-zero eigenvalues, 13 small errors |
| K3a | One closed-form check | The grid of the check, not the labels |
| K3p-2 | The SDP did not agree | A memory window of 6 s is too short (12 s gives 4.7 %) |
| K4a-fit, K4b-fit | The linear fits | Held-out R² below the limit |
| K4c-s, K8-s | Smoke tests, by one cell or 0.07 points | Noise of single cells |
| K2-0 | A control that is not a control | A wrong first value of `s` in two files |
| K7-1 | Not a failure of a check: the expectation "flies oscillate" was wrong | none |

## Figures (planned)

1. Φ(t) for one "calm A" and one "calm B" pathway, with the all-pass witness. (From K1 data.)
2. K1: the fraction of "calm B" for each model of family I, sorted, with the 14 models of metabolism marked.
3. K1-m: the motifs of the "calm B" pathways (opposite-sign paths, negative feedback).
4. The data: for each data set, the label counts (calm A, calm B, unresolved), on one axis.

The figures follow `dataviz` rules and come from one script, `paper_k/make_figures.py`.

## Decisions for the user

1. The title (two choices above, or another).
2. The author line: the same as papers D, E, F and J?
3. The venue: arXiv first (q-bio.MN or physics.bio-ph), then a journal. Our proposal: *PLoS Computational Biology* or
   *Physical Review E*.
4. Sections 5 and 6 (K5 and the swimmers) can go to an appendix, to keep the paper short.

## Size

About 8 pages plus the appendix. The paper uses only results that exist now. It needs no new runs.
