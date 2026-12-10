# Long jobs of niche K

`run_cluster.py` runs the tasks of `experiments/e42_k1_biomodels.py` (K1, the sieve of BioModels),
`experiments/e43_k1_noise_floor.py` (K1n, the calm test of K1 with a noise floor) and
`experiments/e41_k5_criterion.py` (K5, Theorem 4 on the systems of niche J) on all cores. The rules are in `docs/K.md`.
They were committed before any run. The instructions for the person who runs the zip are in `LEGGIMI.md`.

| Job | Tasks | Core-hours (run of 2026-12-10, 4-core PC) | Output of one task |
|---|---|---|---|
| k1 | 1076 (K1a and one task for each model) | 1.9 (one task: 44 min) | entry status, labels and margins of each pathway, checks K1b to K1e |
| k5j1 | 48 (50 J1 systems each) | 0.13 | points, residues, label, checks K5a and K5c, witness |
| k5j3 | 2000 (500 J3 networks each) | 7.4 | label of each network (K5f) |
| k1n | 1076 (K1n-a and one task for each model) | 0.5 | robust calm labels and M(1) of each pathway |

On the 4-core PC, k1, k5j1 and k5j3 took 2.35 h and k1n took 13 min.

**Data.** `fetch_biomodels.py` checks the SHA-256 of the fixed list `data/biomodels_curated_manifest.tsv`
(`46b52036c6b8765abfbca6c2fe1c0f68cc28c1fcc9c1dfbada6097959d102a22`). Then it downloads one fixed version of each of the 1075 curated models from biomodels.org and checks
the size and the SHA-256 of each file against the list (the values come from the BioModels API). The models go to
`cluster/data/biomodels_curated/`. `make_biomodels_manifest.py` built the list on 2026-12-10.

**Analysis (on the home PC).** Unzip the result file in the repository root (the zip holds the folder
`cluster_out_k/`), then:

```
python experiments/e42_k1_biomodels.py --analyze cluster_out_k
python experiments/e43_k1_noise_floor.py --analyze cluster_out_k
python experiments/e41_k5_criterion.py --analyze cluster_out_k --j3n cluster_out_j/j3n
```

K5f needs `cluster_out_j/j3n/`, the output of the job j3n of niche J (`python cluster/run_cluster.py --jobs j3n --out
cluster_out_j`, about 220 core-hours). It is not in the bundle. Without it, the K5 analysis stops with an error.

Each task writes `<out>/<job>/<task>.json` atomically, so a stopped run restarts without loss. `--part k/n` splits the
tasks by a hash of their names. `--pack` writes `results_cluster_out_k_<host>.zip`.

**Build the zip.** `python cluster/make_bundle.py` writes `cluster_bundle_<date>.zip` with the code and
`SHA256SUMS.txt`.
