# Long jobs of niche K

`run_cluster.py` runs the tasks of `experiments/e42_k1_biomodels.py` (K1, the sieve of BioModels) and
`experiments/e41_k5_criterion.py` (K5, Theorem 4 on the systems of niche J) on all cores. The rules are in `docs/K.md`.
They were committed before any run. The instructions for the person who runs the zip are in `LEGGIMI.md`.

| Job | Tasks | Core-hours on the test PC | Output of one task |
|---|---|---|---|
| k1 | 1076 (K1a and one task for each model) | about 4 | entry status, labels and margins of each pathway, checks K1b to K1e |
| k5j1 | 48 (50 J1 systems each) | below 1 | points, residues, label, checks K5a and K5c, witness |
| k5j3 | 2000 (500 J3 networks each) | about 14 | label of each network (K5f) |

**Data.** `fetch_biomodels.py` checks the SHA-256 of the fixed list `data/biomodels_curated_manifest.tsv`
(`46b52036c6b8765abfbca6c2fe1c0f68cc28c1fcc9c1dfbada6097959d102a22`). Then it downloads one fixed version of each of the 1075 curated models from biomodels.org and checks
the size and the SHA-256 of each file against the list (the values come from the BioModels API). The models go to
`cluster/data/biomodels_curated/`. `make_biomodels_manifest.py` built the list on 2026-12-10.

**Analysis (on the home PC).** Unzip the result file into `cluster_out_k/`, then:

```
python experiments/e42_k1_biomodels.py --analyze cluster_out_k
python experiments/e41_k5_criterion.py --analyze cluster_out_k --j3n cluster_out_j/j3n
```

Each task writes `<out>/<job>/<task>.json` atomically, so a stopped run restarts without loss. `--part k/n` splits the
tasks by a hash of their names. `--pack` writes `results_cluster_out_k_<host>.zip`.

**Build the zip.** `python cluster/make_bundle.py` writes `cluster_bundle_<date>.zip` with the code and
`SHA256SUMS.txt`.
