# The base: what this project already has (read this first)

One independent researcher, one PC (3 cores, 16 GB RAM, one older GPU), Python, open data. No lab, no money.
Everything below exists in this repository. You can read any file (read only).

## The question

When can a living system throw away part of a signal and lose nothing? "Semantic information" (Kolchinsky and Wolpert
2018) is the part of the information about the environment that keeps a system viable. The rest is "wasted bits".
We ask it with causal interventions: a filter H on the input that cannot see the future and has |H| <= 1.

## The theory we own

- **Theorem 4** (`docs/proofs_k/PROOFS.md`, paper K). For a linear viability V(H) = Re sum_j b_j H(s_j), with points
  s_j in the right half plane, wasted bits exist if and only if Phi(t) = Re sum_j b_j s_j/(s_j^2 + t^2) is negative at
  some t. The proof is constructive: an all-pass filter is the witness.
- **Calm signal** (autocovariance = positive mixture of decaying exponentials). Wasted bits exist for some calm signal
  if and only if the Laplace transform K(lambda) of the pathway kernel changes sign on (0, inf). "Calm A" = one sign,
  every bit counts. "Calm B" = a real zero in the right half plane (non-minimum phase), some bits are useless.
- **One oscillating mode**: wasted bits exist if and only if |phase of K| + angle of the mode > pi/2.
- **Paper E**: for *E. coli* chemotaxis every bit counts. Exact causal optimum when a loss delta of the drift is
  allowed: e_C(delta) is within 2.5 % of (1-delta)^2. A semidefinite program (SDP, Tanaka form) finds the optimum for
  any signal. With a Gaussian signal every bit counts also for a non-linear receptor (Proposition 5, Wiener/Bussgang).
  With unequal prices per frequency the cheapest filter saves up to 56 % more than a plain gain.
- **Paper J**: the used flow U_C = smallest learning rate (above the scrambled one) that a causal filter allows with the
  same viability. Proved: U_C <= heat rate q_X. Loose: 0.2 to 3 % of the heat. A tighter bound (Matsumoto, Sasa, Dechant)
  gains a factor 1.7 to 5. U_C <= chemical entropy production is FALSE in general (65 counterexamples, `docs/T5.md`).
  1 ATP = about 27 bits.
- **Paper D**: F_free = the fraction of the viability gain that an agent with ZERO information keeps (a blind agent).
- **Lemma**: negative feedback alone never gives calm B. It needs two paths of opposite sign (incoherent), or an unstable part.

## The measured facts we own

- BioModels sieve (K1): 4778 signal-to-output pathways in 87 curated models. 25.9 % are calm B, in 53 of 87 models.
  99.8 % of these come from two paths of opposite sign. But only 28 % of the incoherent pathways are calm B, and no simple
  rule says which. 82 % of the calm B pathways are in 14 models of METABOLISM (glycolysis, pentose phosphate, red blood
  cell, Calvin cycle). Non-curated models: 37 %. Oscillating models (Floquet): 23 %.
- With a viability "cancel a push" (a variance) 91 % of helpful cases can carry wasted bits.
- The wiring diagram alone decides only 1 to 6 % of the pathways (`docs/SG.md`).
- PEtab models with fitted data: about half of the calm B labels depend on the parameters. One model (SalazarCavazos, EGFR
  phosphorylation) gives almost all robust calm B pathways (`docs/PE.md`).
- *E. coli* stages: CheY-P passes 95 % of the kinase bits, one motor 42 % (`docs/E7.md`).
- One million random chemical networks: 397 607 of 428 574 helpful networks have H = 1 as the only filter that keeps the viability.
- A yes/no score "the sensor helps" ranks survival better (0.82) than U_C (0.70).
- The Rochester forager and Kuramoto agent: a blind slow forager keeps 30 % of the gain. An Euler integrator explains the
  published Kuramoto numbers. The forager threshold is 11 % below the geometric prediction, NOT explained.
- CLD (Causal Leverage Density) rates passive rocks above active oscillators in 169 of 240 choices.
- The transfer entropy bound of semantic information fails after the first step in 16 % of one family (`docs/G.md`).

## The data tests that gave NO discovery (do not propose them again as they were)

*E. coli* kinase 4 s (K2) and 15 min (S3E): calm A. ERK with random light (K4a), Msn2 (K4b), NF-kB and cell cycle (K4c),
NF-kB in macrophages (K4d): calm A or no answer. Antibiotic mother machine (K8): too noisy. Flies in smoke (K7): calm
signals. Retina (S1R): 29.5 % of resolved cells waste bits of natural movies, but only because they remove the mean.
Yeast 10 factors x 3 stresses (S2Y): one candidate, Sfp1 with H2O2. Mouse visual system, 646 neurons (S4C): 3 %, no trend.
Main lesson: single cells are noisy, windows are short, and the covariance viability is often the wrong one.

## Tools and data that are ready to use

- Code: `src/vlife/` (Gaussian information, first-passage times, OU worlds, Rochester agents, Gray-Scott), `semcontrols/`
  (package with negative controls), `experiments/e41` (Theorem 4), `e42` (sieve), `e47` (SDP), `e51` (path signs),
  `e61` (limit cycles), `e64` (ATP price), `e72` (path weight sampling), `e85-e87` (PEtab), `e35` (random networks).
- Data on the disk: 1075 curated BioModels files and 1474 non-curated, results of K1 per pathway (`results/e42*`,
  `cluster_out_k/`), 35 PEtab problems, eQuilibrator, 1 million random networks (`cluster_out_j/`), Karamanlis-Gollisch
  retina (15 GB), Granados yeast, Keegstra *E. coli*, Allen Barcoding (40 GB), ERK/Msn2/NF-kB/fly/ampicillin data.
- Docs: `docs/K.md`, `K1*.md`, `J.md`, `E*.md`, `D*.md`, `T3-T5.md`, `S*.md`, `PE*.md`. The papers: `paper_{d,e,f,j,k}/main.tex`.

## The open doors, as we see them

1. Why are only 28 % of incoherent pathways calm B, and why mostly metabolism?
2. No measured cell yet shows a clean calm B in a signal that matters to it.
3. The theorem is linear, with one input, one output and a linear viability.
4. Wasted bits exist in principle, but nobody measured HOW MANY for real signals, or what they cost.
5. The price U_C is loose, and it does not predict fitness.
6. The forager threshold of paper D is not explained.
