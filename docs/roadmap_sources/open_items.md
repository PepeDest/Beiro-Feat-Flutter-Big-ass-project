# Open items of the variational_life project (branch niche-k, state of 2026-12-10)

Read-only review. No file of the repository was changed. Line numbers refer to the files on branch `niche-k`
(commit 7f84391). "Blocks" means: blocks the arXiv upload of the named paper. The gate of the project itself is in
`docs/ARXIV_GUIDA.md:10-15` and `docs/EMAIL_BOZZE.md:6-12`.

Types: paper fix, new experiment, theory, reproducibility, outreach.
Sizes: hours (under 1 day), days, weeks.

---

## 0. Cross-cutting items (all four papers)

| ID | Source | Description | Type | Size | Blocks | Depends on |
|---|---|---|---|---|---|---|
| X1 | `paper_*/main.tex` "Code and data" (e.g. `paper_e/main.tex:272`, `paper_j/main.tex:524`); `git log origin/main..niche-k` | The papers link to the GitHub repository, but `origin/main` (cdf00b0, 2026-12-09) has none of the revised papers or their code: `paper_d/`, `paper_e/`, `paper_f/`, `paper_j/`, `e38b_j_referee.py`, `e39_e_causal.py`, `e40_e_exact.py`, the proofs and all of niche K live only on `niche-k` (17 commits ahead, no PR). A reader who opens the link does not find the cited files. | reproducibility | hours | **yes, all four** | user OK for a PR and a merge (or cite a tag or a commit hash in the papers) |
| X2 | `paper_j/paper_j_overleaf.zip` (built 2026-12-09 22:52) vs `paper_j/main.tex` (commit 5122c88, 2026-12-10) | The Overleaf/arXiv zip of paper J is stale: its `main.tex` does not have the U_C tolerance note (0 hits for "K5" in the zip, 1 in the file). The guide tells the user to upload this zip. The other three zips match their `main.tex`. | paper fix | hours (minutes) | **yes, J** | none |
| X3 | `paper_d/main.tex:17-18`, `paper_e/main.tex:18-19`, `paper_f/main.tex:15-16`, `paper_j/main.tex:25-26` | The LaTeX source has "DRAFT ... Status: not compiled on this PC (no TeX)". arXiv publishes the source, and the status is false (Tectonic builds `main.pdf`). Remove or update the comment. | paper fix | hours (minutes) | no (recommended before upload) | none |
| X4 | `docs/ARXIV_GUIDA.md:3-4` | The guide still says "no TeX on this PC, no paper compiled". Section 0 (line 20-30) says the opposite. | paper fix (doc) | hours (minutes) | no | none |
| X5 | `docs/ARXIV_GUIDA.md:52-54` | arXiv can ask for an endorsement in `physics.bio-ph` (or the chosen category). No endorser is named. | outreach | days (waiting) | **yes, the first upload** | user, a contact |
| X6 | `docs/ARXIV_GUIDA.md:56-62`; `refs.bib` entries `Beiro26a`, `Beiro26b` (`paper_d/refs.bib:10-11`, `paper_f/refs.bib:10-11`, `paper_j/refs.bib:18-19`, `paper_e/refs.bib:5`) | The companion papers `paper/` (Beiro26a) and `paper_bc/` (Beiro26b) are cited as "Companion paper" with only a GitHub link. Neither folder has a `main.pdf`, and their arXiv status is not recorded. Paper F builds on Beiro26a/b (the flux cut, the C2 result), and paper J on Beiro26b (the closed forms, `semcontrols`). Decide: post them first, or keep the GitHub link. The cross-citations Beiro26c/d/f also need arXiv IDs after the upload (a v2). | outreach / paper fix | days | no (the guide says the link is enough) | user decision |
| X7 | `paper_d/main.tex:253`, `paper_e/main.tex:274`, `paper_f/main.tex:166`, `docs/ARXIV_GUIDA.md:69-76`, `docs/REVIEW_RESPONSES.md:14,28,41` | All three referees asked for a serious repository name and a permanent DOI. The answer was "see ARXIV_GUIDA", and the papers say "a permanent archive with a DOI will follow before journal submission". Not done. | reproducibility | days | no for arXiv, yes for a journal | X1, a Zenodo account |

---

## 1. Paper E (E. coli, "every bit counts")

| ID | Source | Description | Type | Size | Blocks | Depends on |
|---|---|---|---|---|---|---|
| E1 | `docs/ARXIV_GUIDA.md:15`, `docs/EMAIL_BOZZE.md:8,18-48` | The proof check of Theorems 1 and 2 (email 1, `paper_e_proofs_check.zip`) is not done. The email is not sent. | outreach / theory | days to weeks (waiting) | **yes, E** (project gate) | user sends email 1 |
| E2 | `paper_e/main.tex:256-260` | Stale after K5. The text says the theorem "does not apply directly" to the variance viability of the companion study (paper J). Corollary 4.3 of `docs/K.md:76-87` now applies it: 1367 of 1388 helpful J1 systems are case (a), where H = 1 is the only causal garbling of any class (`docs/K.md:127`). The sentence can now give the reason, not only an analogy. | paper fix | hours | no | T1 (Theorem 4 checked), or a "numerical, post hoc" label. K5a failed as written (`docs/K.md:124`) |
| E3 | `paper_e/main.tex:227-233` (control with cos Ωτ) | Upgrade, not an error. Corollary 4.2 (`docs/K.md:65-74`) gives the exact threshold. A light check in this review (closed form, central Table S1 values) gives the timing margin Ω* = 0.87 rad/s (Ω*/λ = 1.01) at τ1 = 0.05 s, 0.90 at τ1 = 0.01 s, 0.79 at τ1 = 0.22 s. This agrees with the E6 values (e_C(0) = 1 at Ω = 0.5, < 1 at Ω = 1). The paper can state "if and only if Ω > 0.87 rad/s" in place of a result of three filter families. Post hoc. | paper fix / theory | hours | no | T1 |
| E4 | `paper_e/main.tex:21, 256-257`; `docs/K.md:396, 410-415` | Check against K1: **no contradiction.** Paper E claims "every bit counts" only for a completely monotone signal and K̂(λ) > 0 (Theorem 1, Corollary 1, Limits at 262-265). K1/K1n find that about 26 % of the signal pathways of BioModels (family I, 25.9 % in 53 of 87 models at F = 10) have a sign change of K̂ on (0, ∞), so the positivity condition fails there. The risk is a reader who generalizes the title. Suggest one sentence in the Discussion: the condition is not generic (it fails in about 1 in 4 model signal pathways, K1). Also the E. coli M(1) ≈ 1.01 lies between the median (0.79) and the upper quartile (1.26) of family I, so E. coli is typical for oscillating signals. | paper fix | hours | no | K1 family I result is robust only by post-hoc checks and K1n (K1b, K1c, K1d failed as written) |
| E5 | `paper_e/main.tex:41-42, 244-246`; `results/e40_e_exact.json` | Provenance gap. "within 2.5 % of (1 − δ)² for δ ≤ 0.5" is not in any result file: E7 saved δ up to 0.2 only (gap 1.3 %). The 0.5 comes from the figure script (`paper_e/make_figures.py:44`). A light run in this review confirms the claim: relative gap 1.3 %, 1.7 %, 2.1 %, 2.5 % at δ = 0.2, 0.3, 0.4, 0.5. Add these δ to the result file, or say "for δ ≤ 0.2: 1.3 %". | reproducibility / paper fix | hours | no | none |
| E6 | `paper_e/main.tex:262-265` (Limits) | Open: one median cell; the viability is a covariance, not the measured drift; linear motor response; Theorem 2 (exact optimum) only for one decay rate. A multi-rate exact optimum is not derived. | theory / new experiment | days to weeks | no | none |
| E7 | `docs/EMAIL_BOZZE.md:11,106-130` | Email 4 to Mattingly, Machta and Emonet (opinion on the result) is not sent. | outreach | hours (to send) | no | E1 |

## 2. Paper J (used flow U_C)

| ID | Source | Description | Type | Size | Blocks | Depends on |
|---|---|---|---|---|---|---|
| J1 | `docs/ARXIV_GUIDA.md:14`, `docs/EMAIL_BOZZE.md:8` | Proof check (email 1) not done. | outreach / theory | days to weeks | **yes, J** (project gate) | J2 |
| J2 | `paper_j/main.tex:192-208` (Proposition 2, static information), `paper_j/main.tex:463-465` ("The full proofs ... are in PROOFS.md"), `paper_j/proofs/PROOFS.md` (last change 2026-12-09 16:50) | The proof package is older than the referee changes. `PROOFS.md` has no proof of the paper's Proposition 2 (l(H) = B_hh(e^{2I} − 1)), and its numbering differs from the paper (its "Proposition 2" is "l_X is the learning rate"). `check_proofs.py` does not check the new identity. Update the file, the script and `paper_j_proofs_check.zip` before email 1. | paper fix / theory | hours | **yes, J** (through J1) | none |
| J3 | `paper_j/main.tex:518-521`; `docs/K.md:141-161` | The U_C tolerance note. Numbers agree with K.md (101 networks, 0.024 %, rise ≤ 1.2 × 10⁻¹², U_C too small there). Three small fixes: (a) say "a check after the data" (K5f failed as written, the cause is post hoc); (b) "428 574 helpful networks" are the networks that enter K5f (ok, helpful, nonzero channel), not all helpful networks; (c) 3 more networks (k = 39022, 109846, 255597) have a "helpful" flag that is grid noise (`docs/K.md:151-155`), not mentioned. | paper fix | hours | no | none |
| J4 | `paper_j/main.tex:521` ("We did not run the J3 statistics again"); `semcontrols/src/semcontrols/usedflow.py:71` (`tol = 1e-12 * (1 + abs(vt1))`) | Fix the absolute feasibility tolerance of `used_flow` (make it relative, or 0), recompute U_C for the 104 networks, and run the J3 statistics again. Then the note can go. The public package `semcontrols` still ships the tolerance. | new experiment / reproducibility | hours to days | no | none |
| J5 | `docs/K.md:157-161` (side note), J4/J4c in `docs/J.md` | The tolerance can also act in J4 and J4c (evolution), where U_C is the score. Not checked. | new experiment | hours | no | J4 |
| J6 | `paper_j/main.tex:434-438` ("A richer causal class ... may give U_C more room. We did not test them") | Stale after K5. K5d/K5e (`docs/K.md:127-128`) test it in J1: in 1367 of 1388 helpful systems (case (a)) no causal filter of any class keeps the viability except H = 1, so a richer class gives no room. In the 21 case (b) systems, the all-pass witness gives a smaller learning rate than the first-order optimum in 10, so there U_C of class C is an upper bound. In J3, 30 876 of 428 574 networks are case (b) (`docs/K.md:129`), where the same holds. Update the sentence (post hoc). | paper fix | hours | no | T1, K5a failed as written (grid), so label as post hoc |
| J7 | `paper_j/main.tex:136-140`, `docs/REVIEW_RESPONSES.md:23`, `docs/H.md:246-247` | Referee J point 4: the S_Z/q_X = 500 example under a tolerance (keep 99 % of the gain) is not tested. The search code exists (`e31b_h3_search.py`). | new experiment | hours | no | none |
| J8 | `paper_j/main.tex:447-448`, `docs/REVIEW_RESPONSES.md:26`, `docs/J.md:668-669` | Referee J point 5: no screen of the condition number of S over all J3 networks. q_X can be 15 % wrong in bad cases. | new experiment | days (cluster) | no | none |
| J9 | `paper_j/main.tex:279-281, 380-382`, `docs/REVIEW_RESPONSES.md:22` | U_C ≤ σ_chem holds in all 381 778 networks (largest ratio 0.67), but it is not proved. | theory | weeks | no | none |
| J10 | `paper_j/main.tex:207-208` | U_C is not tested with a non-scalar or non-Markov environment, where the learning rate and the static information differ. | new experiment | days | no | none |
| J11 | `paper_j/main.tex:436` | A tolerance on the viability for U_C is not tested (also referee point 2). | new experiment | days | no | J4 |
| J12 | `paper_j/main.tex:438-439` | "A lineage that tunes its sensor ... specializes" is a reading, not tested. | new experiment | days | no | none |
| J13 | `paper_j/main.tex:506-507`, `docs/J.md:644-646` | J4c is inconclusive. A new design needs a band relative to the final network and no speed limit. | new experiment | weeks (cluster) | no | none |
| J14 | `paper_j/main.tex:236-237`, `docs/J.md:182, 239` | Classes A and Z give only upper bounds (J1d and J1d-r failed). A global optimizer is open; work was stopped by rule. | theory / new experiment | weeks | no | none |
| J15 | `paper_j/main.tex:526-527` | "The raw cluster output (1.3 GB) is available from the author." No archive. | reproducibility | days | no (yes for a journal) | X7 |
| J16 | `paper_j/abstract_arxiv.txt` | 1897 of 1920 characters. Any new sentence in the abstract (for example for J4 or J6) needs a cut. | paper fix | hours | no | none |

## 3. Paper D (zero-information controls)

| ID | Source | Description | Type | Size | Blocks | Depends on |
|---|---|---|---|---|---|---|
| D1 | `docs/REVIEW_RESPONSES.md:37`, `docs/EMAIL_BOZZE.md:10,75-105`, `docs/ARXIV_GUIDA.md:13` | Email 3 to Sowinski, Frank and Ghoshal (open choices, six questions) is not sent. The gate is "their answer, or 3 weeks of waiting". | outreach | weeks (waiting) | **yes, D** (project gate) | user sends it |
| D2 | `paper_d/main.tex:187-193, 207`, `docs/REVIEW_RESPONSES.md:36`, `docs/D.md:171` | Referee D point 1b: no sweep over the open choices (wall rule, fuel cap, integrator, jump rule, degree law). | new experiment | days to weeks (cluster) | no | D1 (the answer can make it smaller) |
| D3 | `paper_d/main.tex:188-191` | The discrete-step cause of D1c (vΔt = 0.6 at v = 30) is a hypothesis. A targeted run at v = 30 with Δt = 0.005 tests it cheaply. | new experiment | hours to days | no | none |
| D4 | `docs/D.md:175` | No claim that the published numbers are wrong before the authors answer. The paper follows this; keep it so in any revision. | paper fix (guard) | — | no | D1 |

## 4. Paper F (CLD map)

| ID | Source | Description | Type | Size | Blocks | Depends on |
|---|---|---|---|---|---|---|
| F1 | `paper_f/main.tex:123-128, 155-156`, `docs/REVIEW_RESPONSES.md:40` | The bias mechanism (plug-in bias grows with the cells that the law fills) is a reading, not tested. The bias group of the run already exists, so a post-hoc check (bias against the number of filled cells, rocks against oscillators) is cheap. | new experiment | hours | no | none |
| F2 | `paper_f/main.tex:155` | One family of units and one scrambled bit. Higher dimensions need a non-histogram estimator. | new experiment | weeks | no | none |
| F3 | `docs/EMAIL_BOZZE.md:12,132-147` | Email 5 to Bartlett and Sowinski (optional) not sent. | outreach | hours | no | none |
| F4 | `docs/ARXIV_GUIDA.md:12, 17` | Paper F has no blocker of its own. It is the first to upload. | — | — | only X1, X2-type checks, X5 | X1, X5 |

## 5. Niche K (results of 2026-12-10, no paper yet)

| ID | Source | Description | Type | Size | Blocks | Depends on |
|---|---|---|---|---|---|---|
| T1 | `docs/K.md:14-63` | Theorem 4 (Herglotz–Nevanlinna, "if and only if") and Corollaries 4.1-4.3 have no expert check, no `PROOFS.md` and no check script. The proof of Corollary 4.1 ("a choice of weights gives V(1) > 0 and Ψ < 0 (or Φ(0) < 0)") is a sketch. The boundary case (min Φ = 0 or Ψ = 0) is open (line 50-51). E2, E3, J6 and all of K rest on it. | theory | days | no (only if E2/E3/J6 go into E or J) | none |
| K1-a | `docs/K.md:267` | K1b failed (81 % < 95 %). Post hoc: roadrunner `getFullJacobian()` was not a good reference; J depends on the step in 21 models. Open: a better reference (automatic differentiation or symbolic Jacobian from the SBML). | new experiment | days | no | none |
| K1-b | `docs/K.md:268, 305-315` | K1c failed (187 points, largest error 5 × 10²⁸³). Post hoc: 47 coupled points sit at the precision limit of double arithmetic. Open: a pre-registered re-check with the log-scale split integral and only coupled pathways, or extended precision. | new experiment | days | no | none |
| K1-c | `docs/K.md:269, 317-321` | K1d failed (5 points near the cone boundary). Post hoc: a finer ε grid finds the witness. Open: a rerun with the fine grid as a written rule. | new experiment | hours | no | none |
| K1-d | `docs/K.md:337` | Open item of the post-hoc checks: a calm test with a noise floor. **Done** as K1n (`docs/K.md:339-415`). | — | done | — | — |
| K1-e | `docs/K.md:401-403` | The robust M(1) of family II is a lower bound, not a finding (many pathways have no resolved point at z). A resolved oscillating test is open. | new experiment | days | no | none |
| K1-f | `docs/K.md:231, 283-284` | D4: the 1290 family-I pathways with "calm B" are in the result file, but nobody has looked at them (which motifs: incoherent feed-forward, adaptation, negative feedback?). This is the biological content of K1. | new experiment (analysis) | days | no | none |
| K1-g | `docs/K.md:183-184` | A Zenodo copy of the 1075 BioModels files (with a DOI) is "a separate step", not done. | reproducibility | hours to days | no | X7 |
| K1-h | `docs/K.md:417-421` | Not claimed: other viabilities than the covariance; non-linear response; models are not cells. A second viability (for example a variance as in J) is open. | new experiment | days | no | none |
| K5-a | `docs/K.md:124, 131-134` | K5a failed (largest error 6.45 × 10⁻⁴ > 10⁻⁴). Post hoc: the J grid sets the error (a 10× finer grid gives 6.4 × 10⁻⁶). The threshold was too tight. Report as a failed rule in any text that uses K5. | paper fix (when K5 is used) | — | no | — |
| K5-b | `docs/K.md:129, 141-161` | K5f failed (104 networks). Causes found post hoc: the `used_flow` tolerance (101, see J4) and a label rule that cannot see r ≡ 0 (3). Open: fix the label rule (an absolute floor relative to Var(target)), then re-label. | reproducibility / new experiment | hours | no | J4 |
| K2 | `docs/ROADMAP_K.md:30, 54` | Single-cell FRET test in E. coli (Dryad, Moore et al.). Not started. Risk: the data measure the kinase, not the swimming of the same cell. | new experiment | weeks | no | papers on arXiv first (`ROADMAP_K.md:56`), large download with user OK |
| K3 | `docs/ROADMAP_K.md:31, 52` | Forward-backward swimmers (P. putida, V. alginolyticus, negative velocity correlation). Not started. Phase 1 of the roadmap, the fastest (minutes of compute) and the clearest message. Corollary 4.2 gives the test directly. Risk: raw data may not be open. | new experiment | days | no | T1, papers on arXiv first |
| K4 | `docs/ROADMAP_K.md:32, 54, 65-66` | Pulsing ERK in human and mouse cells (LINCS, Dryad, Zenodo). Not started. Needs a pre-fixed "survival" and a check of the LINCS terms of use. | new experiment | weeks | no | T1, data licence check, user OK for large downloads (up to 31 GB) |
| K6 | `docs/ROADMAP_K.md:34` | Movebank animal tracks. Put aside by the roadmap (no food map, so no F_free). | new experiment | weeks | no | a food map |
| KP | `docs/ROADMAP_K.md:36-43` | No paper on K yet. Theorem 4 + K1n (family I: 26 %, robust) + K5 make a short paper ("a law or an exception"). | paper (new) | weeks | no | T1, K1-f, honest report of K1b/K1c/K1d/K5a/K5f failures |

## 6. Reproducibility (repository)

| ID | Source | Description | Type | Size | Blocks | Depends on |
|---|---|---|---|---|---|---|
| R1 | `requirements.txt`, `pyproject.toml:10` | The main requirements have no versions at all (numpy, scipy, scikit-learn, matplotlib, numba, pyopencl). They do not list libroadrunner, which K1 needs. Only `cluster/requirements.txt` pins `libroadrunner==2.12.0` (with numpy>=2.0, scipy>=1.11, numba>=0.60 as lower bounds). No lock file with the exact versions of the runs. | reproducibility | hours | no | none |
| R2 | `git ls-files` | No LICENSE file. The code is public but legally not reusable. | reproducibility | hours | no (recommended before the papers point readers to it) | user choice of licence |
| R3 | `.gitignore` (`cluster_out*/`), `DATA.md:24-36` | `cluster_out_j/` (1.3 GB) and `cluster_out_k/` (about 1 GB) are not in git and have no archive. The J3/J4 and K numbers cannot be checked from the raw output without the author. | reproducibility | days | no | X7 |
| R4 | `README.md:54` | The README says 75 tests. There are no tests for the K code (`e41`, `e42`, `e43`) or for the residue formula of K5. | reproducibility | days | no | none |
| R5 | `docs/code_review.md:71` | "6 settings of S1 and S2c still to redo" (5 November). Check that `docs/RERUN.md` closed this. | reproducibility | hours | no | none |

## 7. Older programme (S0-S6, niches A, B, C, G, H). These feed `paper/` and `paper_bc/`, not the four papers

| ID | Source | Description | Type | Size |
|---|---|---|---|---|
| O1 | `docs/A.md:247` | A4 (structure-level decomposition) is open. | new experiment | days |
| O2 | `docs/A.md:33` | The bead-spring example of the paper is not done. | new experiment | days |
| O3 | `docs/A.md:451` | The split factor 4w(1 − w) and the scaling by diag S: other choices not tested. | new experiment | days |
| O4 | `docs/B.md:441`, `docs/G.md:179` | S_TE ≤ D_T* is numerical after the first step. A proof, or the cases where TE ≤ DT holds, is open (G4 proof part). | theory | weeks |
| O5 | `docs/H.md:196` | Post-hoc observation 2 (İ_s ≤ q_X) untested (H3 searched it). | theory | days |
| O6 | `docs/LIMITATIONS.md:1-5`, `docs/S2.md:125, 208` | The rock counterexample with a sharper rock test, and a "dissipation that builds the structure" term, are not done. | new experiment | weeks |
| O7 | `docs/S1.md:36, 153` | Second half of H3 ("R is explained by features") never tested. | new experiment | days |
| O8 | `docs/S3.md:26, 102` | A switching environment, and a delayed-information reading, not done. | new experiment | days |
| O9 | `docs/S4.md:97`, `docs/S5.md:120-121` | Birth rule from resources; submodularity test; finite-data detector at stronger drives. Not done. | new experiment | days |
| O10 | `docs/S6.md:87, 95, 97, 184, 387`, `docs/ROADMAP.md:157-163`, `docs/night_log.md:12` | Crowding as a cause of heredity; real selection on division rate; link of the trait to Φ; error threshold with more generations; why the faster type survives better than mean field (the edge hypothesis S6e failed). | new experiment | weeks |
| O11 | `docs/C.md:51` | Whether CLD has a plateau or a threshold (Fig. 1). | new experiment | days |

---

## 8. Answer to the specific check: are the papers stale after K (2026-12-10)?

1. **Paper J, U_C note (`main.tex:518-521`).** The numbers agree with `docs/K.md:141-161`. Fix the wording (J3) and
   rebuild the stale zip (X2). Optionally run J4 and remove the note.
2. **Paper J, "richer causal class ... we did not test" (`main.tex:436-437`).** Now partly tested by K5 (J6). Not wrong,
   but stale.
3. **Paper J, "the only feasible point of class C is H = 1" (976 of 988, 94.3 %).** Still right for class C. K5 is
   consistent: 1376 = 1367 (a) + 9 (b), and 1388 − 1376 = 12 = 21 − 9.
4. **Paper E vs K1 (26 % calm B).** No contradiction (E4). The theorem is a sufficient condition with K̂ > 0, and K1
   counts pathways where K̂ changes sign. One sentence of context is advisable so that the title is not read as a law.
5. **Paper E, "the theorem does not apply directly" to the variance viability (`main.tex:259-260`).** Stale after
   Corollary 4.3 (E2).
6. **Paper E, oscillating control (`main.tex:227-233`).** Consistent with Corollary 4.2 (Ω* ≈ 0.87 rad/s lies between
   the tested 0.5 and 1 rad/s). Can be made exact (E3).
7. **Papers D and F.** K does not touch them.

## 9. What blocks arXiv, by paper

| Paper | Blockers |
|---|---|
| F | X1 (merge or a cited commit), X5 (endorsement, first upload only) |
| D | X1, D1 (email 3 and the answer or 3 weeks), X5 if first |
| J | X1, X2 (stale zip), J2 then J1 (proof package update, then the proof check) |
| E | X1, E1 (proof check) |
