# Paper D: arXiv source

How much viability needs no information? Zero-information controls for two agent models of semantic information. Source of the results: `docs/D.md`, `docs/D2open.md` (the sweep over the open choices), `results/e27_*` and `results/e81_*`. This paper and paper F were one paper (`paper_df`) until a referee report on 2026-12-09 asked to split them.

| File | What |
|---|---|
| `main.tex` | The paper (LaTeX, `article` class, 11 pt, 1 inch margins, single column) |
| `refs.bib` | The bibliography. arXiv runs BibTeX on it |
| `figures/` | The figures (PDF for pdfLaTeX, PNG to look at) |
| `make_figures.py` | Makes the figures from the result files. Run it from the repository root |
| `abstract_arxiv.txt` | The abstract as plain ASCII text for the arXiv abstract field (limit 1920 characters) |

## Build the PDF

On Overleaf: upload `paper_d_overleaf.zip`, then compile with pdfLaTeX. With a TeX distribution, from this folder:

```bash
pdflatex main
bibtex main
pdflatex main
pdflatex main
```

## Upload to arXiv

1. Make a `.zip` of `main.tex`, `refs.bib` and `figures/`. Do not include `.aux`, `.log` or `.pdf` files. `paper_d_overleaf.zip` is
   this zip.
2. Title: copy it from `main.tex`. Do not write it in capital letters.
3. Authors: `Alexander Beiro`.
4. Abstract: paste `abstract_arxiv.txt`. Do not write the word "Abstract".
5. Categories: `physics.bio-ph` as primary, with `nlin.AO` and `q-bio.PE` as cross-lists.
6. Comments field: "N pages, 1 figure. Pre-registered. Code and data at the URL in the paper". Replace N with the page count of the Overleaf PDF.
7. A first submission to a category needs an endorsement from an arXiv author in that area.
8. The companion papers are cited as `Beiro26c` and `Beiro26f` in `refs.bib`. When they have arXiv numbers,
   add `eprint={...}` and `archivePrefix={arXiv}` to each entry.

The code and data link in the paper must point to a public repository.
