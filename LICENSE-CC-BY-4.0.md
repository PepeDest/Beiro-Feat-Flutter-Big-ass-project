# Licence of the texts, figures and data

Copyright (c) 2026 Alexander Beiro

The texts, figures and data of this repository are licensed under the Creative Commons Attribution 4.0
International licence (CC BY 4.0). The full legal text is at https://creativecommons.org/licenses/by/4.0/legalcode .

You can copy, share and change this material for any purpose, also for commercial use, if you give credit (cite the
paper or the repository), give a link to the licence, and say if you made changes.

## Which licence applies to which file

| Files | Licence |
|---|---|
| Code: `*.py` files, `src/`, `semcontrols/`, `experiments/`, `cluster/`, `tests/`, and the PBS scripts | MIT (file `LICENSE`) |
| Texts: `docs/`, `README.md`, `DATA.md`, the `*.md` files, and the paper sources `paper*/main.tex` and `refs.bib` | CC BY 4.0 |
| Figures and data: `paper*/figures/`, `paper*/main.pdf`, `results/`, `results_shipped/` | CC BY 4.0 |

## Data of other people

Some files come from other people and keep their own licence:
- The BioModels files (`cluster/data/biomodels_curated/`, not in git) are CC0. The manifest
  `cluster/data/biomodels_curated_manifest.tsv` lists them with their SHA-256.
- Any other data that a step downloads has its licence and DOI in the `docs/*.md` file of that step.
