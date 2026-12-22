# Paper K (short paper): draft 5

Every bit counts, or not: a test for wasted information in biochemical models and in seven data sets. The plan is
`docs/KP_OUTLINE.md`. The numbers come from `docs/K.md`, `docs/K1m.md`, `docs/K1r.md`, `docs/K2.md`, `docs/K3.md`,
`docs/K4.md`, `docs/K4c.md`, `docs/K4d.md`, `docs/K7.md`, `docs/K8.md`, `docs/K1x.md`, `docs/K1e.md`, `docs/K1o.md`,
`docs/K1v.md`, `docs/K1p.md`, `docs/SR.md`, `docs/SG.md`, `docs/PE.md`, `docs/PEz.md`, `docs/PEm.md` and their files in
`results/`.

Draft 3 (2026-12-16) adds the non-curated models (K1-x), the oscillating models (K1-o), the models with events or
rate rules (K1-e, no verdict), a second viability (K1-v), the price in ATP (K1-p), *P. putida* (K3p) and the exact
labels of K5.

Draft 4 (2026-12-22) adds two groups of checks made after draft 3:

- **The diagram alone (`docs/SG.md`).** A path search certifies only 5.7 % of family I and 3.9 % of family II. Nine
  pathways look coherent and still carry the label "calm B": all nine come from a dropped edge under the relative
  threshold, and all nine become incoherent with the exact zero pattern of the Jacobian.
- **The parameter uncertainty of measured data (`docs/PE.md`, `PEz.md`, `PEm.md`).** On the PEtab benchmark
  collection, 2816 pathways keep the real zero in at least 95 % of the sampled parameter sets, in 3 of the 6 problems
  that count. Half of the pathways that are "calm B" at the best fit do not keep the label. PEz and PEm add no model.

Draft 5 (2026-12-23) adds the reading of a published step response (`docs/SR.md`) and corrects draft 4:

- Draft 4 said that three pathways of family I have K = 0 and still carry the label "calm B". Only one is in family I,
  two are in family II, and none of them is "calm B" with the noise floor of the paper
  (`experiments/e84_sg_labels_posthoc.py`). The sentence is out.
- Draft 4 called the 4730 pathways of SG "resolved". They are the pathways of 86 models, not the 4730 resolved pathways
  of K1n. The two numbers are equal by chance.
- The rules of SG that failed, and the PEtab problem that failed the simulator check, are now in the table of failed
  rules. The checks after the run have that label.
- The text on PE now says that half of the labels depend on the parameters.
- The author list of the PEtab paper (Schmiester 2021) had wrong names. It now matches Crossref.

| File | What |
|---|---|
| `main.tex` | The paper (LaTeX, `article` class, 11 pt, 1 inch margins) |
| `refs.bib` | The bibliography. The data set entries come from the Crossref and DataCite records of their DOIs |
| `figures/` | The figures (PDF) |
| `make_figures.py` | Makes the figures. Run it from the repository root |
| `main.pdf` | The compiled draft (11 pages, with the proof appendix from `docs/proofs_k/PROOFS.md`) |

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
