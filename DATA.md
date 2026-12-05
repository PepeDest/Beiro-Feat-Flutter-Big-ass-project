# Data of the project

This file lists every data set of the project, where it is, and how to check it. Written 2026-12-05.

Git holds the code, the docs, the reports (`*.md`), the result values (`*.json`), the figures and the run logs. Git does
not hold the large files below. They stay in this folder only, and `.gitignore` excludes them. Make a copy of them
before you delete or move this folder.

## Check the large files

`data_checksums.sha256` holds the SHA-256 of 29 large files. To check them, run this command in Git Bash, in this folder:

```
sha256sum -c data_checksums.sha256
```

Each line must end with `OK`.

## Large files (not in git)

| Path | Size | What | Used by |
|---|---|---|---|
| `results_cluster_out_macchina1.zip` | 17.9 MB | The output of cluster machine 1 (part 1/2): 5085 files | Niches D, F, G3 |
| `results_cluster_out_macchina2.zip` | 17.9 MB | The output of cluster machine 2 (part 2/2): 5093 files | Niches D, F, G3 |
| `cluster_out/` | 120 MB | The two zips above, unzipped: `d1/`, `d2/`, `f/`, `g3/`. Each machine had a `machine.json` and a `progress.log`. Here they are `machine_part1.json`, `progress_part1.log` and so on | `experiments/e27_d_rochester.py`, `e28_f_cld_map.py`, `e29_g_te_dt.py` |
| `cluster_out_smoke/` | 1.8 MB | The smoke test of the cluster code on this PC. Not results | — |
| `cluster_bundle_20261127.zip` | 0.1 MB | The code and data that we sent to the cluster machines (`cluster/make_bundle.py`) | `cluster/LEGGIMI.md` |
| `results/e3_dataset*.pkl` | 12 files, 10 to 42 MB each | The simulated trajectories of E3 and its variants | `experiments/e3_*`, `docs/RERUN.md` |
| `results/e5_*.pkl`, `e6*.pkl`, `e10_*.pkl` to `e18_*.pkl`, `e26_*.pkl` | 13 files | The simulation data of the other experiments | the script with the same number |
| `results_shipped/e3_dataset.pkl` | 20.6 MB | The E3 data that came with the original zip | `docs/RESULTS.md` |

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
| J | `docs/J.md`, `docs/ROADMAP_J.md` | `results/e33_*`, `e33b_*`, `e33c_*`, `e34_*` |
| Paper | `paper/`, `paper_bc/` | `paper_bc/figures/` |

## The next cluster runs

The cluster runs of niche J (J3, J4) write to new folders (`cluster_out_j3/`, `cluster_out_j4/`), so they do not mix
with `cluster_out/` of niches D, F and G.
