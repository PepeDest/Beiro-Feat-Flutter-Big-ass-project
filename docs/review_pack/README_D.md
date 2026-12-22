# Paper D: files for the review

`paper_D.pdf` is the paper. `rules/` has the rules, written before the runs, with the results added after them. The dates
of the commits are in the public repository that the paper names, on the branch `niche-k`.

| File | One row is | Columns |
|---|---|---|
| `data/forager_curves.csv` | one noise level of one forager set | speed `v`, sensing radius `R`, noise `eta`, mean life (time unit S/mu), standard error, number of runs |
| `data/forager_sets.csv` | one forager set | the fitted threshold with its 95 % interval, Eq. (4), the life at eta = 0 and 1, Eq. (11), F_free of the blind and of the deaf agent |
| `data/kuramoto_means.csv` | one graph, coupling and noise level | mean and standard deviation of the order parameter r over the runs. `kind` is `agent`, `no_agent` or `still_agent` |
| `data/kuramoto_runs.csv` | one run | r of each single run, for eta = 0, eta = 1, no agent and the still agent |
| `data/json/` | | the stored results of the sweep (`e81`), the time step (`e63`) and the four other models (`e66`, `e67`, `e68`, `e76`) |

F_free of the forager is (V_blind - 0.5) / (V(eta = 0) - 0.5). The efficacy is 1 - mean r (agent) / mean r (no agent).
F_free of the Kuramoto agent is the mean efficacy over the couplings at eta = 1, divided by the same mean at eta = 0.

Not in the package: the single lives of the forager (the runs stored only the mean, the standard error and quantiles).
