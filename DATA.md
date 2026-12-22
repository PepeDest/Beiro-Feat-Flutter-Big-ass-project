# Data of the project

This file lists every data set of the project, where it is, and how to check it. Written 2026-12-05, updated
2026-12-10 (the raw zips and old bundles moved to `archive/`, and niche K added).

Git holds the code, the docs, the reports (`*.md`), the result values (`*.json`), the figures and the run logs. Git does
not hold the large files below. They stay in this folder only, and `.gitignore` excludes them. Make a copy of them
before you delete or move this folder.

## Check the large files

`data_checksums.sha256` holds the SHA-256 of 30 large files. To check them, run this command in Git Bash, in this folder:

```
sha256sum -c data_checksums.sha256
```

Each line must end with `OK`.

## Large files (not in git)

| Path | Size | What | Used by |
|---|---|---|---|
| `archive/zips/results_cluster_out_macchina1.zip` | 17.9 MB | The output of cluster machine 1 (part 1/2): 5085 files | Niches D, F, G3 |
| `archive/zips/results_cluster_out_macchina2.zip` | 17.9 MB | The output of cluster machine 2 (part 2/2): 5093 files | Niches D, F, G3 |
| `cluster_out/` | 120 MB | The two zips above, unzipped: `d1/`, `d2/`, `f/`, `g3/`. Each machine had a `machine.json` and a `progress.log`. Here they are `machine_part1.json`, `progress_part1.log` and so on | `experiments/e27_d_rochester.py`, `e28_f_cld_map.py`, `e29_g_te_dt.py` |
| `archive/zips/results_cluster.zip` | 344 MB | The output of the niche J run on 8 PBS jobs of 72 cores (2026-12-09): 31 009 files | Niche J (J3, J4, J4c) |
| `cluster_out_j/` | 1.3 GB | The zip above, unzipped: `j3n/` (2000), `j3s/` (25 000), `j4/` (2000), `j4c/` (2000), 8 files `machine_<k>of8.json` and `progress.log` | `experiments/e35_j3_crn.py`, `e36_j4_evolve.py`, `e37_j4c_chem.py` |
| `cluster_out_j/j3n_tolfix/` | 560 MB | Made on this PC, not in a zip: j3n again with the relative tolerance of `used_flow` (2000 files, step J3-tol of `docs/J.md`). Run `python experiments/e44_j3_tolfix.py --j3` to make it again | `experiments/e44_j3_tolfix.py` |
| `archive/zips/cluster_bundle_20261205.zip`, `archive/zips/cluster_bundle_20261208.zip` | 0.2 MB each | The code for the niche J run. The 2026-12-08 zip is the one that ran | `cluster/LEGGIMI.md` |
| `archive/smoke/cluster_out_smoke/`, `archive/smoke/cluster_out_k_smoke/` | 2 MB | The smoke tests of the cluster code on this PC. Not results | — |
| `archive/zips/cluster_bundle_20261127.zip` | 0.1 MB | The code and data that we sent to the cluster machines (`cluster/make_bundle.py`) | `cluster/LEGGIMI.md` |
| `results/e3_dataset*.pkl` | 12 files, 10 to 42 MB each | The simulated trajectories of E3 and its variants | `experiments/e3_*`, `docs/RERUN.md` |
| `results/e5_*.pkl`, `e6*.pkl`, `e10_*.pkl` to `e18_*.pkl`, `e26_*.pkl` | 13 files | The simulation data of the other experiments | the script with the same number |
| `results_shipped/e3_dataset.pkl` | 20.6 MB | The E3 data that came with the original zip | `docs/RESULTS.md` |
| `cluster/data/biomodels_curated/` | 187 MB | The 1075 BioModels files of niche K (`python cluster/fetch_biomodels.py` downloads them and checks each SHA-256 against the manifest) | `experiments/e42_k1_biomodels.py`, `e43_k1_noise_floor.py` |
| `cluster_out_k/` | about 1 GB | The run of niche K on this PC (2026-12-10): `k1/`, `k1n/`, `k5j1/`, `k5j3/`, `posthoc_k1/`, the outputs before the fix of rule 2 in `before_rule2_fix/`, and the logs in `logs/` | `experiments/e41_*`, `e42_*`, `e43_*`, `posthoc_*` |
| `archive/zips/cluster_bundle_20261210.zip` | 0.3 MB | The first bundle of niche K. Out of date (old data list, no K1n) | — |
| `data_open/equilibrator/` | 1.3 GB | The local cache of eQuilibrator, for the price of a bit in ATP (K1-p) | `docs/K1p.md` |
| `data_open/k2/`, `k4a/`, `k4b/`, `k4c/`, `k4d/`, `k7/`, `k8/` | 276 MB, 1.1 GB, 597 MB, 36 MB, 43 MB, 1.7 GB, 63 MB | The open data sets of K2, K4, K7 and K8. The source, the licence and the checksums are in the docs | `docs/K2.md`, `K4.md`, `K4c.md`, `K4d.md`, `K7.md`, `K8.md` |
| `data_open/petab/` | 82 MB | The PEtab benchmark collection, 35 problems, BSD-3-Clause. The checksum of the zip is in `docs/PE.md` | `experiments/e85_pe_*.py` |
| `cluster_out_pe/`, `cluster_out_pez/`, `cluster_out_pem/` | 13 MB, 0.5 MB, 48 MB | The runs of PE, PEz and PEm on this PC (2026-12-21, 2026-12-22) | `docs/PE.md`, `PEz.md`, `PEm.md` |
| `data_s1/` | 15 GB | Karamanlis and Gollisch 2023, retina, G-Node DOI 10.12751/g-node.ejk8kx, CC BY-SA 4.0. The authors ask for a note if we use it in a paper | `docs/S1R.md`, `S1N.md` |
| `data_s2/` | 112 MB | Granados et al. 2018, yeast, Edinburgh DataShare DOI 10.7488/ds/2214, CC BY 4.0 | `docs/S2Y.md` |
| `data_s3/` | 43 MB | Keegstra et al. 2017, *E. coli*, the source data of eLife 6:e27455 | `docs/S3E.md` |
| `data_s4/` | 40 GB | Allen OpenScope "Barcoding", DANDI 000563, CC BY 4.0, the 14 session files | `docs/S4C.md` |
| `cluster_out_s1/`, `cluster_out_s1n/`, `cluster_out_s4/` | 14 MB, 2.3 MB, 4.0 MB | The runs of phase 7 on this PC | `docs/S1R.md`, `S1N.md`, `S4C.md` |
| `archive/zips/paper_overleaf.zip` | — | An old Overleaf zip of `paper/` | — |
| `archive/k1_install/` | 300 MB | The files that installed libroadrunner on this PC (`k1_data/`, `k1_wheel/`) | — |

`archive/` holds files that the work does not need any more. Nothing in the code reads from it.

**Check of `cluster_out/` (2026-12-05).** The 10 174 task files in `cluster_out/` are equal, byte for byte, to the files
in the two zips. Only the 4 files of the machines have new names (`_part1`, `_part2`), because both zips have a
`machine.json` and a `progress.log`.

## Data in git, by niche

| Niche | Docs | Results |
|---|---|---|
| S0 to S6, A, B, C | `docs/S*.md`, `docs/A.md`, `docs/B.md`, `docs/C.md` | `results/e0_*` to `results/e26_*` |
| D, F, G | `docs/D.md`, `docs/F.md`, `docs/G.md` | `results/e27_*`, `e28_*`, `e29_*` (from `cluster_out/`) |
| H | `docs/H.md` | `results/e31_*` |
| I | `docs/I.md` | `results/e32_*` |
| J | `docs/J.md`, `docs/ROADMAP_J.md` | `results/e33_*`, `e33b_*`, `e33c_*`, `e34_*`, and `e35_*` to `e38_*` (from `cluster_out_j/`) |
| K | `docs/K.md`, `docs/ROADMAP_K.md`, `docs/K1*.md`, `K2.md` to `K8.md` | `results/e41_*`, `e42_*`, `e43_*` (from `cluster_out_k/`) |
| E (past the linear case) | `docs/E6.md`, `E7.md`, `E8.md` | `results/e39_*`, `e40*`, `e69*`, `e70*`, `e71_*`, `e72_*` |
| SR, SG | `docs/SR.md`, `docs/SG.md` | `results/e83_*`, `e84_*` |
| PE, PEz, PEm | `docs/PE.md`, `PEz.md`, `PEm.md` | `results/e85_*`, `e86_*`, `e87_*` (from `cluster_out_pe/`, `cluster_out_pez/`, `cluster_out_pem/`, not in git) |
| S1 to S4 (phase 7) | `docs/S1R.md`, `S1N.md`, `S2Y.md`, `S3E.md`, `S4C.md` | `results/e77_*` to `e80_*`, `e82_*` (from `cluster_out_s1/`, `cluster_out_s1n/`, `cluster_out_s4/`, not in git) |
| Ideas of the agent search | `docs/IDEE_2026-12-22.md` | no calculation, no data |
| Papers | `paper/`, `paper_bc/`, `paper_d/`, `paper_e/`, `paper_f/`, `paper_j/`, `paper_k/` | `paper_*/figures/`, `paper_*/main.pdf` |

## The cluster run of niche J (2026-12-09)

The run of J3, J4 and J4c wrote to its own folder (`cluster_out_j/`), so it does not mix with `cluster_out/` of niches
D, F and G. Eight PBS jobs shared one output folder on the cluster disk. The runner writes a task file only when the
task has no error, and all 31 000 task files are present. The 8 jobs wrote to one `progress.log` at the same time, so
the log lost lines (it has 11 031 zero bytes). Use the task files, not the log, as the record of the run.
