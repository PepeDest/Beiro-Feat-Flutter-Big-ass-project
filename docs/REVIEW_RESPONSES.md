# Responses to the referee reports of 2026-12-09

Three referee reports came on 2026-12-09, one for each draft (E, J, D+F). All three asked for a major revision. This
file lists each point, our check, and the change. Checks after the data are marked "post-hoc".

## Paper E (E. coli chemotaxis)

| # | Point | Our check | Change |
|---|---|---|---|
| 1 | Class Z is not causal, so "the causal value lies between e_A and e_Z" does not follow | Correct. Scratch checks with two causal families found no causal filter that keeps the drift, except H = 1 | New Theorem 2 (docs/E2.md): for a signal with a completely monotone autocovariance and K̂(λ) > 0, H = 1 is the only causal garbling that keeps the viability. So e_C = 1 exactly. New Theorem 3: the exact causal optimum for a loss δ. Tests E4 to E7, with rules fixed before the runs. New title and abstract |
| 2 | The title overstates 44 %, which is non-causal and depends on τ1 | Correct | The title no longer has 44 %. The causal result e_C = 1 does not depend on any parameter (Corollary 1) |
| 3 | The kinase-level efficiency and the behavioural 0.66² are different stages | Correct | The Discussion now says that the match has no meaning. Corollary 1 covers any further causal stage with a positive kernel, for example a motor low-pass filter |
| 4 | The shallow-gradient form of the information rate needs a derivation | Correct | Two lines in Sec. 2 show the expansion of the logarithm |
| minor | Self-containedness, repository name and DOI, table typo | Correct | The model and the classes are now defined in the text. The old table is gone. DOI: see docs/ARXIV_GUIDA.md |

## Paper J (used flow)

| # | Point | Our check | Change |
|---|---|---|---|
| 1 | For a scalar OU environment, l(H) = B_hh (e^{2I(X;h)} − 1) for every causal H | Correct. Post-hoc check on 848 880 networks: median relative error 2 × 10⁻¹⁴ | New Proposition 2 with proof. Lemma 1 follows from it. The text says that U_C is a difference of static informations in this setting |
| 2 | The ρ = 0.70 benchmark is not fair: U_C uses the viability gate | Correct. Post-hoc: the yes/no gate alone gives ρ = 0.816. Among helpful networks, U_C 0.447 against l(1) − l(0) 0.434. H* = 1 in 94.3 % of networks with U_C > 10⁻⁹ | New paragraph and a fourth bar in Fig. 2b. The abstract, the introduction and the discussion no longer say that U_C predicts the value where the learning rate fails |
| 3 | "Heat rate" is the LNA medium entropy production, and the bound is not by σ_chem | Correct. U_C ≤ σ_chem holds in all 381 778 networks with U_C > 10⁻⁹ (largest ratio 0.67), but it is not proved | The text now says both things |
| 4 | The S_Z/q_X = 500 example is fragile | Correct in substance | J7 (`docs/J7.md`, 2026-12-14): with a tolerance of 99 % of the gain the ratio falls to 28 at the old point, but a new search finds 406. A relative tolerance does not give a bound. The text now says so |
| 5 | Censoring of stiff networks | Post-hoc: U_C > 10⁻⁹ in 40.7 % of skipped and 46.2 % of simulated networks | New paragraph |
| 5 | The J4 partial correlation omits λ | Post-hoc: with λ as a second control, the partial ρ is −0.21 [−0.230, −0.192] (was −0.43) | New paragraph |
| 5 | Conditioning screen of q_X | Not done | Listed as a limit |
| minor | J4c is inconclusive | Agreed | Moved to Appendix B as an inconclusive attempt |
| minor | Self-containedness, DOI | Agreed | The homeostat family is defined in Sec. 3. DOI: see docs/ARXIV_GUIDA.md |

## Paper D+F (zero-information controls and CLD)

| # | Point | Our check | Change |
|---|---|---|---|
| structure | Split into two notes | Agreed | `paper_d` (controls and replication) and `paper_f` (CLD map) |
| 1a | The target lock of the forager is missing | Our code has the lock (flag τ in docs/D.md and `e27_d_rochester.py`). The text did not say so | Paper D now lists the five steps of the forager with the lock, and Table A1 has a row for it |
| 1b | No sweep over the open choices | Done on 2026-12-19 (docs/D2open.md): the controls stay the same in 14 variants, and an Euler integrator explains the Kuramoto efficacy | Paper D updated on 2026-12-19: new paragraph and Table 3 (the sweep), abstract, discussion and limits |
| 1c | Ask the original authors | Agreed | Email 3 in docs/EMAIL_BOZZE.md, now with a sixth question on the lock. Not sent yet |
| 2 | The pass criterion is not a semantic test | Agreed | Paper F reads the result in two ways: as a sign of driven organization (the AUC test) and as a semantic measure (CLD should be zero for both classes, and it is positive) |
| 3 | No equations for the rocks and oscillators | Correct | Paper F Sec. 2 gives the SDEs, the parameter laws, the start states and the death rules |
| minor | Why the bias helps the oscillators | Agreed | Paper F has a short reading of the mechanism, marked as not tested |
| minor | DOI | Agreed | See docs/ARXIV_GUIDA.md |
