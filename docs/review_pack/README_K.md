# Paper K: files for the review

`paper_K.pdf` is the paper. `rules/` has the rules, written before the runs, with the results added after them.

| File | One row is | Columns |
|---|---|---|
| `data/family_I_pathways.csv` | one pathway of family I | BioModels id, output species, input, the label "calm B" with no noise floor and with the noise floor (F = 10), and 1 if the pathway is unresolved |
| `data/family_II_by_model.csv` | one model | the number of pathways of family II, of resolved ones, and of calm B among them |
| `data/diagram_check_9730.csv` | one pathway of the diagram check | the class from the signs of the Jacobian, and the label with no noise floor |
| `data/petab_models.csv` | one PEtab problem | status, simulator check, valid samples, pathways, calm B at the best fit, and the robust counts |
| `data/PROOFS.md` | | the long form of the proofs |
| `data/json/` | | the stored results of each step |

"calm B" means that the transfer function changes sign on the positive real axis. The headline of the paper is the share
of calm B among the pathways with `unresolved_noise_floor_10` = 0.

Not in the package: the models (they are public in BioModels and in the PEtab benchmark collection) and the data of the
seven experiments (they are public, with the DOI in the references). The numbers of these experiments are in `data/json/`.
