# K1-p: the heat of the reactions of K1, with eQuilibrator

Written 2026-12-14, before the run. Step K1-p of `docs/ROADMAP_NEXT.md` (phase 4). The user agreed to the download
of the eQuilibrator data on 2026-12-14.

## Why

K1 gives a label to each pathway (calm A or calm B, families I and II), but no price. The second law prices heat. With
the Gibbs energies of eQuilibrator, each reaction of a K1 model at its steady state has a heat rate
q_j = −J_j ΔG'_j (J_j the net flux, ΔG'_j the Gibbs energy of the reaction at the steady state concentrations).
K1-p asks: how many reactions of K1 can get a price, do the models obey the second law, and are the reactions that
feed "calm B" pathways (family II) more or less dissipative than the others?

## Software and data

- A separate environment `.venv_eq` (Python 3.12, made with uv, not in git): equilibrator-api 0.8.1,
  equilibrator-cache 0.8.1.post1, component-contribution 0.8.0, libroadrunner 2.12.0 (the version of K1),
  python-libsbml 5.22.0.
- The full compound database `compounds.sqlite` (Zenodo doi:10.5281/zenodo.4128543, 1 337 335 808 bytes,
  MD5 9b66b85a886926d09755a66a3b452b6b, checked by the library and by us), in `data_open/equilibrator/` (not in git,
  `experiments/eq_env.py` sets the folder). The mini database for KEGG and BiGG comes with the package.
- Conditions: the defaults of eQuilibrator (pH 7.5, ionic strength 0.25 M, pMg 3, 298.15 K).
- A test (at pH 7.0, not the run conditions): ATP hydrolysis gives ΔG'° = −27.4 ± 0.3 kJ/mol.

## Method

Code: `experiments/e64_k1p.py`. The set: the 283 K1n models with the status "ok".

1. **Steady state.** The code path of K1 (rule 2 of `e42.load_model`): roadrunner with the moiety analysis, the same
   tolerance and the same fall-back. Concentrations of the floating and boundary species, net reaction rates J.
2. **Compounds.** Each species gets the first annotation (bqbiol:is or bqbiol:isVersionOf) that eQuilibrator knows,
   in the order KEGG compound, ChEBI, BiGG metabolite, MetaNetX.
3. **Units.** The concentration in mol/L from the SBML units of the species (the substance must be in moles, the
   compartment size in litres or cubic metres). Else "units_unknown".
4. **A reaction gets a price ("priced")** if:
   all its reactants and products (not the modifiers) have a compound, no compound occurs twice (a transport
   reaction), the units are known, the reaction is balanced for eQuilibrator (`is_balanced()`), the uncertainty of
   ΔG'° is at most 20 kJ/mol, and all concentrations (except water and H+) are above 0.
   Then ΔG' = ΔG'° + RT Σ ν ln c (eQuilibrator `dg_prime` with the abundances set), and q_j = −J_j ΔG'_j. The units
   of q_j are kJ/mol times the flux units of the model. So q_j is compared only inside one model.
5. **Labels.** From the K1n output (family II, F = 10). A reaction is "B" if it is the input of at least one resolved
   calm B pathway, "A" if it has resolved pathways and none is calm B.

## Rules (fixed before the run)

| # | Question | Rule |
|---|---|---|
| K1p-1 | How much of K1 gets a price? | Descriptive: the number of models with at least one priced reaction, the number of priced reactions, and the reasons for the others |
| K1p-2 | Do the models obey the second law? | Descriptive: the number and the fraction of priced reactions with J ΔG' > 0 and \|ΔG'\| > 2 σ (a flux against its Gibbs energy) |
| K1p-3 | Do the reactions of calm B pathways dissipate more? | Models with at least one priced "B" and one priced "A" reaction. In each model, the percentile rank of q_j among its labelled priced reactions. S = (mean percentile of the "B" reactions) − (mean percentile of the "A" reactions), pooled. A permutation test of the labels inside each model (10 000 permutations, seed 20261214), two-sided. "dissipate more" if p < 0.05 and S > 0, "dissipate less" if p < 0.05 and S < 0, "no evidence" otherwise. Fewer than 10 models: "not testable" |
| K1p-4 | The price of a bit | Descriptive: ΔG' of ATP hydrolysis at 1 mM (eQuilibrator `physiological_dg_prime`), in bits: −ΔG'/(RT ln 2) |

## Expectation (before the run)

A smoke test on 12 models (statuses only, no labels and no Gibbs energies looked at): 1 of 12 models has priced
reactions (5 reactions), and most reactions are "not_mapped" (signalling models with proteins) or "not_balanced"
(kinetic models often leave out cofactors). So we expect few priced reactions, about 20 to 40 models with at least
one, and K1p-3 "not testable". K1p-2: a few reactions against the second law, because kinetic models do not always
use thermodynamic data. K1p-4: about 28 bits for one ATP at 1 mM (the roadmap value).

## Results

Run of 2026-12-14, 15:00 to 15:03, one process. Output `cluster_out_k/k1p/` (not in git), verdicts
`results/e64_k1p.json`, log `results/e64_k1p_run.log`. All 283 models reach the steady state of K1.

| # | Result | Verdict |
|---|---|---|
| K1p-1 | **198 priced reactions in 29 models** (of 7741 reactions). The others: 6674 not mapped, 422 not balanced, 254 with a compound twice, 97 with unknown units, 74 too uncertain, 21 with a zero concentration, 1 empty | descriptive |
| K1p-2 | **23 of 198 priced reactions (11.6 %) run against their Gibbs energy**, in 14 of the 29 models (at most 3 in one model) | descriptive |
| K1p-3 | 9 models with priced "A" and "B" reactions | **not testable** (the rule asks for 10) |
| K1p-4 | ATP hydrolysis: ΔG'° = −29.6 kJ/mol, ΔG' = −46.8 kJ/mol at 1 mM. **One ATP pays for 27.2 bits** (−ΔG'/(RT ln 2)) | descriptive |

**Post hoc (not a verdict):**
- 180 of the 198 priced reactions feed at least one resolved calm B pathway of family II, and only 18 feed calm A
  pathways only. So most reactions with a price can carry wasted bits.
- The statistic of K1p-3 on the 9 models: S = +0.17 (29 "B" and 15 "A" reactions), permutation p = 0.057. This is
  close to the limit, but the rule does not give a verdict with 9 models.

### What K1-p shows

1. eQuilibrator can price only 2.6 % of the reactions of K1 (198 of 7741), in 29 of 283 models. Most K1 models are
   signalling models with proteins, and the metabolic models often leave out cofactors or use lumped reactions.
2. In about one priced reaction of 9, the model runs a flux against its Gibbs energy at the steady state. These
   models do not use thermodynamic data for their rate constants.
3. The price of one bit, from ATP: 1 ATP at 1 mM pays for 27 bits at the Landauer limit (the roadmap value is 28).
4. The question of K1p-3 needs more priced models. A model set with a full mapping (for example the metabolic models
   with BiGG identifiers) is a possible next step.
