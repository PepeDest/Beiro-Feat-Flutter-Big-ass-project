# Paper K (short paper): draft 3

Every bit counts, or not: a test for wasted information in biochemical models and in seven data sets. The plan is
`docs/KP_OUTLINE.md`. The numbers come from `docs/K.md`, `docs/K1m.md`, `docs/K1r.md`, `docs/K2.md`, `docs/K3.md`,
`docs/K4.md`, `docs/K4c.md`, `docs/K4d.md`, `docs/K7.md`, `docs/K8.md`, `docs/K1x.md`, `docs/K1e.md`, `docs/K1o.md`,
`docs/K1v.md`, `docs/K1p.md` and their files in `results/`.

Draft 3 (2026-12-16) adds the non-curated models (K1-x), the oscillating models (K1-o), the models with events or
rate rules (K1-e, no verdict), a second viability (K1-v), the price in ATP (K1-p), *P. putida* (K3p) and the exact
labels of K5.

| File | What |
|---|---|
| `main.tex` | The paper (LaTeX, `article` class, 11 pt, 1 inch margins) |
| `refs.bib` | The bibliography. The data set entries come from the Crossref and DataCite records of their DOIs |
| `figures/` | The figures (PDF) |
| `make_figures.py` | Makes the figures. Run it from the repository root |
| `main.pdf` | The compiled draft (10 pages, with the proof appendix from `docs/proofs_k/PROOFS.md`) |

## Build the PDF

With Tectonic, from this folder: `tectonic main.tex`. With a TeX distribution: `pdflatex main`, `bibtex main`,
`pdflatex main`, `pdflatex main`.

## Note on figure 2

`make_figures.py` reads the per-model files of K1n in `cluster_out_k/k1n/`. That folder is not in git (it is large).
The script prints the totals, and they must match `results/e43_k1_noise_floor.json`: 4730 resolved pathways of family
I, 25.9 % "calm B", 53 models with at least one "calm B" pathway.

## Still to do

- The plain-text abstract for arXiv.
- A read by a second person.
