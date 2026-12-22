# Paper F: files for the review

`paper_F.pdf` is the paper. `rules/` has the rules, written before the runs, with the results added after them.
`rules/C.md` has the rules of the control and of the score.

| File | One row is | Columns |
|---|---|---|
| `data/units_840_scores.csv` | one unit (rock or oscillator) | draw (`seed`), unit number, kind, parameters, life V, tau_star of the draw, and 240 columns with the value of CLD for each choice |
| `data/filled_cells_840.csv` | one unit | the number of filled cells and the bias of the scrambled group at tau_star (80 x 80 cells, 20 000 walkers) |
| `data/json/` | | the stored verdicts of the map (`e28`) and of the two bias tests (`e65`, `e75`) |

A choice column has the name `functional_bins_walkers_time_bias`. Functionals: `js`, `kl_pq`, `kl_qp`, `hel2`, `tv`.
Walkers: `small` is 20 000, `large` is 80 000. Times: `chi3_tau`, `chi1_tau`, `chi3_V`, `own_half` (V/2). Bias: `sub` is
the corrected value, `raw` is the value with no correction.

The score: in each draw, make tertiles of log V, compute P(rock > oscillator) in each tertile with at least 5 units of
each kind, and take the mean. Then take the mean over the 7 draws. The interval is a bootstrap over the draws.
One choice has its lower limit at 0.500, so the counts 169 and 67 can change by one with another random seed.
