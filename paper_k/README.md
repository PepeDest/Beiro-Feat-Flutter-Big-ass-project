# Paper K (short paper): draft 1

Every bit counts, or not: a test for wasted information, applied to 1075 models and seven data sets. The plan is
`docs/KP_OUTLINE.md`. The numbers come from `docs/K.md`, `docs/K1m.md`, `docs/K1r.md`, `docs/K2.md`, `docs/K3.md`,
`docs/K4.md`, `docs/K4c.md`, `docs/K4d.md`, `docs/K7.md`, `docs/K8.md` and their files in `results/`.

| File | What |
|---|---|
| `main.tex` | The paper (LaTeX, `article` class, 11 pt, 1 inch margins) |
| `refs.bib` | The bibliography. The data set entries come from the Crossref and DataCite records of their DOIs |
| `figures/` | The figures (PDF) |
| `make_figures.py` | Makes the figures. Run it from the repository root |
| `main.pdf` | The compiled draft |

## Build the PDF

With Tectonic, from this folder: `tectonic main.tex`. With a TeX distribution: `pdflatex main`, `bibtex main`,
`pdflatex main`, `pdflatex main`.

## Note on figure 2

`make_figures.py` reads the per-model files of K1n in `cluster_out_k/k1n/`. That folder is not in git (it is large).
The script prints the totals, and they must match `results/e43_k1_noise_floor.json`: 4730 resolved pathways of family
I, 25.9 % "calm B", 53 models with at least one "calm B" pathway.

## Still to do

- The full proof of Theorem 1 as an appendix (now in `docs/proofs_k/PROOFS.md`).
- The plain-text abstract for arXiv.
- A read by a second person.
