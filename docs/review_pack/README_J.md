# Paper J: files for the review

`paper_J.pdf` is the paper. `rules/` has the rules, written before the runs, with the results added after them.
`rules/H.md` has the first part (Section 3).

| File | One row is |
|---|---|
| `data/linear_systems_2400.csv` | one linear system of family H or R |
| `data/homeostat_controls_800.csv` | one homeostat, `intact` or without feedback |
| `data/networks_sample_100000.csv` | one chemical network, a random sample of the 500 000 networks of the simulation job |
| `data/networks_counts_by_n_m.csv` | one pair (species, reactions), with counts over all 999 998 networks |
| `data/evolution_linear_20000.csv` | one lineage of linear agents |
| `data/evolution_chemical_10000.csv` | one lineage of chemical networks (Appendix B) |
| `data/PROOFS.md` | the long form of the proofs |
| `data/json/` | the stored results of each step |

Columns: `U_C` is the used flow. `p` and `theta` are the best filter (`p` = 1 and `theta` = 0 is the actual system). `l0` and
`l1` are the learning rates with the scrambled and with the actual channel. `q_X` is the heat rate. `S_Z` is the observed
semantic information. `I_Xh` is the mutual information. `sigma_chem` is the entropy production of the chemistry. `voi_sim`
is ln(survival intact / survival scrambled) with its standard error. It is empty if the network was too stiff. All rates
are in nats per unit time. `lambda` is the price of the heat.

The paper compares U_C with `voi_sim` over the networks with `path` = 1. The sample gives values close to those of the
paper, not the same values. The full table of 500 000 networks is a separate file (`paper_J_networks_all_500000.csv.gz`).
