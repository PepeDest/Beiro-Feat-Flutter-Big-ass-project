# Paper E: files for the review

`paper_E.pdf` is the paper. `rules/` has the rules, written before the runs, with the results added after them.

Most results of this paper are closed forms. A reader can compute them from `data/table_s1.csv` alone. The data come from
Mattingly et al. 2021 (their Table S1). We measured nothing.

| File | One row is | Columns |
|---|---|---|
| `data/table_s1.csv` | one parameter | name, value, unit |
| `data/price_ratios.csv` | one price family and one loss | `rising` or `falling` price, ratio R, corner frequency wc (rad/s), the cost of the optimum and of the plain gain, their ratio |
| `data/receptor_check.csv` | one garbling, signal and gradient (70 cases) | the prediction of Proposition 1, and the simulated ratio with two estimators. `one` and `two` are the number of decay rates |
| `data/PROOFS.md` | | the long form of the proofs |
| `data/json/` | | the stored results: `e30`, `e39`, `e40` (theorems), `e47` (semidefinite program), `e69`, `e72` (receptor), `e70` (stages) |

The checks fixed before the run compare |observed - predicted| with max(3 se, 0.01).

Not in the package: the trajectories of the receptor simulation.
