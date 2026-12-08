# Long jobs of niches D, F and G

`run_cluster.py` runs the heavy tasks of `experiments/e27_d_rochester.py` (D1, D2), `experiments/e28_f_cld_map.py` (F1)
and `experiments/e29_g_te_dt.py` (G3) on all cores. The rules of each job are in `docs/D.md`, `docs/F.md` and
`docs/G.md`. They were committed before any run. The instructions for the person who runs the zip are in `LEGGIMI.md`.

| Job | Tasks | Core-hours on the test PC | Output of one task |
|---|---|---|---|
| d1 | 1606 (8 sets × 200 values of η, and 6 deaf agents) | 42 | mean, SE, quantiles and 1000 bootstrap means of the life |
| d2 | 6528 (3 graphs × 64 couplings × (32 η + no agent + still agent)) | 44 | r of each run, information per kick |
| f | 840 (one unit each) | 57 | 5 functionals × 3 histograms × 2 walker numbers × 2 groups, on 83 times |
| g3 | 1200 (300 systems × 4 values of τ) | 228 | S_TE, D_T* and their sensors on the grid |

Each task writes `cluster_out/<job>/<task>.json` atomically, so a stopped run restarts without loss. `--part k/n` splits
the tasks by a hash of their names. `--pack` writes `results_cluster_out_<host>.zip`.

**Analysis (on the home PC).** Unzip all result files into `cluster_out/`, then:

```
python experiments/e27_d_rochester.py cluster_out
python experiments/e28_f_cld_map.py cluster_out
python experiments/e29_g_te_dt.py cluster_out
```

**Reproducibility.** Each run has its own seed from `numpy.random.SeedSequence` of the task key. The results do not
depend on the number of machines or workers. They can depend on the versions of numpy and numba in the last digits.
`machine.json` records the machine of each part.

**Build the zip.** `python cluster/make_bundle.py` writes `cluster_bundle_<date>.zip` with the code, the data file
`cluster/data/f_units.json` and `SHA256SUMS.txt`.

# Long jobs of niche J (J3, J4 and J4c)

Since 2026-12-05 the default jobs of `run_cluster.py` are the jobs of niche J, with the output in `cluster_out_j/`.
The jobs of niches D, F and G are done. To run them again, give `--jobs d1,d2,f,g3 --out cluster_out`.

| Job | Tasks | Core-hours on the test PC | Output of one task |
|---|---|---|---|
| j3n | 2000 (500 networks each) | about 290 | for each network: the steady state, U_C, l(0), l(1), q_X, σ_X, σ_chem, I(X; h) |
| j3s | 25 000 (20 networks each) | about 830 | for each network: the survival, intact and scrambled, and the variance check |
| j4 | 2000 (10 lineages each) | about 150 | for each lineage: 51 records of the best genome, and the fitness in 6 new environments |
| j4c | 2000 (5 lineages each) | about 550 | for each lineage: 51 records, the fitness in 6 new environments, and the simulation of the start and the final network |

The rules are in `docs/J.md` (J3, J4 and J4c). They were committed before the run. The seeds come from the network or
lineage number, so the results do not depend on the number of machines or workers. `--pack` writes
`results_cluster_out_j_<host>.zip`.

**On a PBS cluster.** `bash cluster/run_linux.sh --setup` on the login node makes `.venv` and runs the smoke test with 2
workers. Then `qsub -v PART=k/8 cluster/pbs_job.sh` for k = 1 to 8 sends 8 jobs, each on one node (72 cores). The 8 jobs
write to the same `cluster_out_j/` on the shared disk. Each task is in one slice only, so no two jobs write the same file.
Each part writes its own `machine_<part>.json`. At the end, `--pack` on the login node makes one zip with all results.

**Analysis (on the home PC).** Unzip all result files into `cluster_out_j/`, then:

```
python experiments/e35_j3_crn.py cluster_out_j
python experiments/e36_j4_evolve.py cluster_out_j
python experiments/e37_j4c_chem.py cluster_out_j
```
